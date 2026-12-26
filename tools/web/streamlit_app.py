"""Streamlit workspace entry point for local and hosted screening."""

from pathlib import Path
import json
import logging
import os
import sys
from time import monotonic
from urllib.parse import urlsplit

import pandas as pd
from requests import HTTPError
import streamlit as st
from streamlit.errors import StreamlitSecretNotFoundError

# Streamlit executes this file directly, including from GitHub checkouts.
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.web import cloud_data
from tools.web.app import DATA_GROUPS, summarize_pair
from tools.web.jobs import Jobs, MAX_CANDIDATES, ONTOLOGY
from tools.web.launch_local import load_data_dir, save_data_dir
from tools.ranking.scoring import assessment_sort_key


APP_DIR = Path(__file__).resolve().parent
DISCOVERY, SPECIFICITY, SAFETY, CATALOGS = DATA_GROUPS.values()
EXPRESSION = (
    "cancer_specificity.parquet", "cancer_cohort_mapping.json",
    "xena_preprocessing_audit.json", "gene_crosswalk_gencode_v23.jsonl",
)
SHARED = (f"raw/{ONTOLOGY}.json", *EXPRESSION, *SAFETY, *CATALOGS)
REQUIRED = {
    "SL": set(SHARED + DISCOVERY),
    "RIPTAC-like": set(SHARED + SPECIFICITY),
    "both": set(SHARED + DISCOVERY + SPECIFICITY),
}
ALLOWED = REQUIRED["both"] | {
    "raw/MG_activity.txt", "raw/PROTAC_activity.txt", "raw/Lysosome-based_TPD_activity.txt",
}
COVERAGE = {"both": "Both targets", "one": "One target", "neither": "Neither", "unknown": "Unknown"}
NUMERIC_RESULT_COLUMNS = (
    "Pair score", "Effect strength", "Safety", "Specificity",
    "Compound suitability", "SL shortlist rank", "RIPTAC-like shortlist rank",
)


@st.cache_resource(show_spinner=False)
def workspace(data_dir, url, checksum, _token):
    """Keep one host-side data directory and worker registry across sessions.

    Returns
    -------
    tuple
        Example: (Jobs(...), Path("data"), None) for an operator-owned directory.
    """
    bundle = cloud_data.provision_data(url, checksum, ALLOWED, _token) if url else None
    local = Path(bundle.name) / "data" if bundle else data_dir
    return Jobs(local, local / "saved_report.json"), local, bundle


@st.cache_data(show_spinner=False)
def demo_report():
    """Read the compact MEL demo. Example: {"eligible_count": 11604, "pairs": [...]}."""
    return json.loads((APP_DIR / "mel_demo.json").read_text(encoding="utf-8"))


def pair_label(pair):
    """Format a pair for a selection widget. Example: 'CDC7 × BRAF · O00311:P15056'."""
    genes = " × ".join(target["gene"] for target in pair["targets"])
    return f'{genes} · {pair["pair_id"]}'


def submit(jobs, kind, request):
    """Start a job and assign it to this browser session. Example: pending='a1…'."""
    try:
        job_id = jobs.start(kind, request)
    except ValueError as error:
        st.error(str(error))
        return
    if job_id is None:
        st.warning("The host is running another search. Try again when it finishes.")
    else:
        st.session_state.pending = job_id
        st.session_state.pending_kind = kind
        st.session_state.pending_started = monotonic()
        st.session_state.pop("job_error", None)
        if kind == "screen":
            st.session_state.screen_started = True
            st.session_state.screen_request = request
            st.session_state.sync_screen_inputs = True
            st.session_state.report_tab = "Pair report"
            st.session_state.saved_demo = False
        else:
            st.session_state.pop("review_report", None)
        st.rerun()


@st.fragment(run_every="2s")
def search_progress(jobs):
    """Poll the active session job. Example: 'Screening target safety'."""
    job_id = st.session_state.pending
    kind = st.session_state.pending_kind
    job = jobs.get(job_id)
    if job and job["status"] == "running":
        elapsed = int(monotonic() - st.session_state.pending_started)
        minutes, seconds = divmod(elapsed, 60)
        estimate = ("Pair search usually takes about 3 minutes."
                    if kind == "screen" else "Conjugation review can take up to 7 minutes.")
        st.info(f'{job["stage"]} · {minutes}:{seconds:02d} elapsed. {estimate}', icon="⏳")
        return
    del st.session_state.pending
    del st.session_state.pending_kind
    del st.session_state.pending_started
    if not job or job["status"] == "error":
        message = job["stage"] if job else "This search is no longer available."
        st.session_state.job_error = (kind, message)
    elif job["kind"] == "screen":
        report = job["result"]
        st.session_state.active_screen_id = job_id
        st.session_state.live_report = {
            "cancer": report["cancer"]["name"],
            "pairs": [
                summarize_pair(pair, report["compounds"], report.get("targets"))
                for pair in report["pairs"]
            ],
            "warnings": report["warnings"],
            "excluded_count": report["excluded_count"],
            "pathway_stats": report.get("pathway_stats", {}),
        }
        st.session_state.pop("review_report", None)
    else:
        st.session_state.review_report = job["result"]["pairs"]
    st.rerun()


def render_local_setup(busy):
    """Choose and retain the local data folder. Example: Path("/research/data")."""
    data_dir = st.session_state.get("local_data_dir")
    if data_dir is None:
        data_dir = load_data_dir(os.getenv("DUALTARGET_DATA_DIR"))
    with st.sidebar.expander("Data folder", expanded=not data_dir.is_dir()):
        with st.form("local_data_settings"):
            folder = st.text_input(
                "Local data folder", value=str(data_dir),
                help="Paste the path to the folder containing raw/ and the processed files.",
            )
            saved = st.form_submit_button("Use this folder", disabled=busy)
        if saved:
            try:
                selected = save_data_dir(folder)
            except (OSError, RuntimeError, ValueError) as error:
                st.error(f"Could not use that folder. {error}")
            else:
                st.session_state.local_data_dir = selected
                if selected != data_dir:
                    for key in ("active_screen_id", "live_report", "review_report",
                                "job_error", "screen_request"):
                        st.session_state.pop(key, None)
                st.rerun()
        st.caption("The folder is remembered for this checkout.")
    return data_dir


def render_screen(jobs, data_dir, busy, local_mode):
    """Render the screening form and host readiness. Example: 'Run screen'."""
    st.sidebar.header("New screen")
    previous = st.session_state.get("screen_request")
    if st.session_state.pop("sync_screen_inputs", False):
        st.session_state.screen_cancer = previous["cancer"]
        st.session_state.screen_limit = previous["limit"]
    st.session_state.setdefault("screen_limit", 20)
    pathway = st.sidebar.selectbox(
        "Pathway", ["both", "SL", "RIPTAC-like"],
        format_func=lambda value: {"both": "Both pathways", "SL": "Synthetic lethality"}.get(value, value),
    )
    missing = sorted(name for name in REQUIRED[pathway] if not (data_dir / name).is_file())
    cancer = st.sidebar.text_input(
        "Cancer name or OncoTree code", placeholder="MEL", max_chars=100,
        key="screen_cancer", disabled=busy,
    ).strip()
    limit = st.sidebar.number_input(
        "Candidates per pathway", min_value=1, max_value=MAX_CANDIDATES,
        key="screen_limit", disabled=busy,
        help=(
            "This is the pre-safety limit for SL pairs and directed RIPTAC-like "
            "orientations. Changing it reuses assessments for the current screen."
        ),
    )
    run = st.sidebar.button("Run screen", type="primary",
                            disabled=busy or bool(missing))
    if missing:
        if local_mode:
            st.sidebar.info("Add the missing files to your data folder to enable live screening.")
        else:
            st.sidebar.info("Live screening is unavailable until the operator provisions the data.")
        with st.sidebar.expander(f"{len(missing)} missing files"):
            for name in missing:
                st.code(name, language=None)
    resize = (
        not busy and not missing and previous
        and " ".join(cancer.casefold().split())
        == " ".join(previous["cancer"].casefold().split())
        and pathway == previous["pathway"] and limit != previous["limit"]
    )
    if run or resize:
        if not cancer:
            st.sidebar.error("Enter a cancer name or OncoTree code.")
        else:
            submit(jobs, "screen", {"cancer": cancer, "pathway": pathway, "limit": limit})


def render_pairs(report, demo):
    """Show metrics and filter pairs. Example: '228 Both targets covered'."""
    pairs = report["pairs"]
    st.subheader(report["cancer"])
    if demo:
        st.caption(f"Saved MEL screen · {len(pairs)} example pairs shown below")
    columns = st.columns(3)
    columns[0].metric("Unique eligible pairs", f'{report.get("eligible_count", len(pairs)):,}')
    covered = report.get("fully_covered_count", sum(pair["coverage"] == "both" for pair in pairs))
    columns[1].metric("Both targets covered", f"{covered:,}")
    shared = report.get("shared_count", sum(pair["shared_compounds"] > 0 for pair in pairs))
    columns[2].metric("Pairs with a shared degrader hit", f"{shared:,}")
    if report.get("excluded_count"):
        st.caption(f'{report["excluded_count"]} candidate records excluded by safety.')
    for warning in report.get("warnings", ()):
        st.warning(warning)

    pathway_stats = report.get("pathway_stats", {})
    for pathway, counts in pathway_stats.items():
        unit = "orientations" if pathway == "RIPTAC-like" else "pairs"
        unique = sum(
            any(item["pathway"] == pathway for item in pair["assessments"])
            for pair in pairs
        )
        passed = f'{counts["eligible"]:,} {unit} passed'
        if unique < counts["eligible"]:
            passed += f" across {unique:,} unique pairs"
        st.write(
            f'**{pathway} completed** · {counts["candidates"]:,} {unit} found · '
            f'{counts["shortlisted"]:,} screened for safety · {passed}'
        )
        if pathway == "RIPTAC-like":
            st.caption(f'{counts["anchors"]:,} qualifying anchors · {counts["effectors"]:,} qualifying effectors')
            if not counts["candidates"]:
                st.info("RIPTAC-like search completed with no anchor–effector orientations.")
    passed_total = sum(counts["eligible"] for counts in pathway_stats.values())
    if passed_total > len(pairs):
        st.caption(
            f"{passed_total:,} assessments passed safety and are grouped into "
            f"{len(pairs):,} unique pairs. A pair can have both anchor–effector "
            "orientations or results from both pathways."
        )
    if not demo:
        with st.expander("How pairs are ranked"):
            st.markdown(
                "- **Effect strength (30%)** uses genetic interaction (GI) for SL "
                "and effector dependency for RIPTAC-like.\n"
                "- **Safety (20%)** uses the lower target safety score for SL "
                "and the anchor safety score for RIPTAC-like.\n"
                "- **Specificity (20%)** uses tumor RNA abundance, coverage, and "
                "tumor-to-normal fold changes for both SL targets or the RIPTAC-like anchor.\n"
                "- **Compound suitability (15%)** uses degrader matches, target-specific "
                "assay evidence, and known structures.\n"
                "- **Evidence tier (15%)** uses the pathway’s cancer-context or biological tier.\n"
                "- **Score status** is Complete when all evidence is available, Provisional "
                "when a score uses incomplete evidence, and Unavailable when nothing can be scored. "
                "Complete assessments rank first.\n"
                "- **SL shortlist rank** and **RIPTAC-like shortlist rank** are the original "
                "positions before safety screening. For a pair with two orientations, "
                "the RIPTAC-like column shows the better shortlist position."
            )

    filter_key = "demo" if demo else st.session_state.get("active_screen_id", "live")
    filters = st.expander("Filter result columns")
    with filters:
        widths = [1.1, 1, 1, 1.5, 1.1] + ([] if demo else [1.1])
        pathway_filter, first, second, pair_filter, coverage_filter, *status_filter = (
            st.columns(widths, gap="small")
        )
        selected_pathway = pathway_filter.selectbox(
            "Pathway", ["All", "SL", "RIPTAC-like", "Both pathways"],
            key=f"{filter_key}:pathway",
        )
        selected_targets = [
            column.multiselect(
                label, sorted({pair["targets"][index]["gene"] for pair in pairs}),
                key=f"{filter_key}:filter:{label}", placeholder="All",
            )
            for index, (column, label) in enumerate(((first, "Target A"), (second, "Target B")))
        ]
        term = pair_filter.text_input(
            "Pair ID", key=f"{filter_key}:pair_search", placeholder="Gene or UniProt",
            help="Search the pair ID, either target gene, or either UniProt accession.",
        ).strip().casefold()
        selected_coverage = coverage_filter.multiselect(
            "Coverage", list(COVERAGE.values()),
            key=f"{filter_key}:filter:Coverage", placeholder="All",
        )
        selected_status = (
            status_filter[0].multiselect(
                "Score status", ["Complete", "Provisional", "Unavailable"],
                key=f"{filter_key}:filter:Score status", placeholder="All",
            ) if status_filter else []
        )
    assessment_pathway = "All" if selected_pathway == "Both pathways" else selected_pathway
    matching_pairs = [
        pair for pair in pairs
        if term in pair_label(pair).casefold()
        and all(not selected or pair["targets"][index]["gene"] in selected
                for index, selected in enumerate(selected_targets))
        and (not selected_coverage or COVERAGE.get(pair["coverage"], "Unknown") in selected_coverage)
        and (
            selected_pathway == "All"
            or (selected_pathway == "Both pathways" and pair["pathway"] == "both")
            or (assessment_pathway != "All" and pair["pathway"] in (assessment_pathway, "both"))
        )
    ]
    rankings = {}
    if not demo:
        rankings = {
            pair["pair_id"]: min(
                (item["ranking"] for item in pair["assessments"]
                 if item.get("ranking")
                 and (assessment_pathway == "All" or item["pathway"] == assessment_pathway)),
                key=assessment_sort_key, default=None,
            )
            for pair in matching_pairs
        }
        if any(rankings.values()):
            matching_pairs.sort(key=lambda pair: (
                *assessment_sort_key(rankings[pair["pair_id"]]),
                pair["cancer_id"], pair["pair_id"],
            ))
        elif assessment_pathway != "All":
            matching_pairs.sort(
                key=lambda pair: pathway_rank(pair, assessment_pathway) or float("inf")
            )
    matches = {pair["pair_id"]: pair for pair in matching_pairs}
    table = pd.DataFrame([
        {
            "Target A": pair["targets"][0]["gene"], "Target B": pair["targets"][1]["gene"],
            "Pair ID": pair["pair_id"], "Pathway": pair["pathway"],
            "Coverage": COVERAGE.get(pair["coverage"], "Unknown"),
            **({} if demo else {
                **ranking_columns(rankings[pair["pair_id"]]),
                "SL shortlist rank": pathway_rank(pair, "SL"),
                "RIPTAC-like shortlist rank": pathway_rank(pair, "RIPTAC-like"),
                "Score status": score_status(rankings[pair["pair_id"]]),
            }),
        }
        for pair in matches.values()
    ])
    if not demo:
        # Keep numeric controls visible so users can clear them after zero hits.
        table = table.reindex(columns=(
            "Target A", "Target B", "Pair ID", "Pathway", "Coverage",
            *NUMERIC_RESULT_COLUMNS, "Score status",
        ))
        with filters:
            table = filter_ranges(table, filter_key)
        if selected_status:
            table = table.loc[table["Score status"].isin(selected_status)]
    if table.empty:
        st.info("No pairs match the current column filters.")
        return
    st.dataframe(table, hide_index=True)
    st.download_button(
        "Export filtered pairs", table.to_csv(index=False),
        "dual-target-pairs.csv", "text/csv", key=f"{filter_key}:export",
    )
    if not demo:
        render_pathway_assessments(
            [matches[key] for key in table["Pair ID"]], assessment_pathway, filter_key,
        )
        key = st.selectbox(
            "Inspect a pair", table["Pair ID"].tolist(),
            format_func=lambda key: pair_label(matches[key]),
        )
        pair = matches[key]
        with st.expander("Explore pair evidence"):
            for target in pair["targets"]:
                count = target["compound_count"]
                label = "degrader match" if count == 1 else "degrader matches"
                st.markdown(f'**{target["gene"]}** · {count} {label}')
                for compound in target.get("compound_evidence", ()):
                    st.write(compound["name"])
                    for measurement in compound["measurements"]:
                        st.caption(measurement)
            for assessment in pair["assessments"]:
                orientation = (
                    f'{assessment["anchor"]} → {assessment["effector"]}'
                    if assessment.get("anchor") else ""
                )
                fields = [assessment["pathway"], orientation]
                if assessment.get("rank"):
                    fields.append(f'Shortlist rank {assessment["rank"]}')
                if assessment.get("evidence_tier") is not None:
                    fields.append(f'Evidence tier {assessment["evidence_tier"]}')
                st.write(" · ".join(filter(None, fields)))
                show_pair_evidence(assessment)


def render_pathway_assessments(pairs, pathway, filter_key):
    """Show and export every eligible assessment behind the visible pair rows.

    Parameters
    ----------
    pairs : list of dict
        Visible pair rows from render_pairs(), with browser assessments.
    pathway : str
        Selected assessment pathway, or "All".
    filter_key : str
        Report identifier used to scope the download button.

    Returns
    -------
    None
        Example display: "Eligible pathway assessments (36)".
    """
    # Retain both directions of a pair as separate rows beneath the pair report.
    rows = [
        {
            "Pair ID": pair["pair_id"],
            "Pathway": item["pathway"],
            "Shortlist rank": item["rank"],
            "Anchor": item["anchor"],
            "Effector": item["effector"],
            "Pair score": ranking_columns(item.get("ranking"))["Pair score"],
            "Score status": score_status(item.get("ranking")),
        }
        for pair in pairs for item in pair["assessments"]
        if pathway == "All" or item["pathway"] == pathway
    ]
    if rows:
        with st.expander(f"Eligible pathway assessments ({len(rows):,})"):
            table = pd.DataFrame(rows)
            st.dataframe(table, hide_index=True)
            st.download_button(
                "Export pathway assessments", table.to_csv(index=False),
                "dual-target-assessments.csv", "text/csv",
                key=f"{filter_key}:assessments_export",
            )


def show_pair_evidence(assessment):
    """Display measurements behind one pathway assessment.

    Parameters
    ----------
    assessment : dict
        Browser assessment assembled by summarize_pair().

    Returns
    -------
    None
        Example display: "Median effector gene effect −0.85 · Dependency coverage 63%".
    """
    # Show original observations and units rather than normalized components.
    interactions = assessment.get("interactions", ())
    if interactions:
        st.dataframe(pd.DataFrame(interactions).rename(columns={
            "cell_line": "Cell line", "depmap_id": "DepMap ID",
            "synergy_score": "GI", "score_method": "Method", "fdr": "FDR",
        }), hide_index=True)
    elif assessment["pathway"] == "SL":
        st.caption("No measured genetic interaction was recorded for this pair.")
    if assessment.get("median_gene_effect") is not None:
        st.write(f'Median effector gene effect {assessment["median_gene_effect"]:.3g}')
    if assessment.get("dependency_coverage") is not None:
        st.write(f'Effector dependency coverage {assessment["dependency_coverage"]:.1%}')
    if assessment.get("status"):
        st.caption(f'Safety evidence · {assessment["status"]}')
    for row in assessment.get("expression", ()):
        measurements = [
            f"{label} {row[field]:.3g}{unit}"
            for field, label, unit in (
                ("tumor_median_tpm", "Tumor median", " TPM"),
                ("healthy_fold_change", "Healthy fold change", "×"),
                ("systemic_fold_change", "Systemic fold change", "×"),
            ) if row.get(field) is not None
        ]
        if row.get("tumor_coverage") is not None:
            measurements.append(f'Tumor coverage {row["tumor_coverage"]:.1%}')
        name = row.get("gene") or assessment.get("anchor") or "Target"
        st.caption(f'{name} expression · '
                   + (" · ".join(measurements) if measurements else "Unavailable"))


def filter_ranges(table, filter_key):
    """Apply inclusive numeric bounds to the displayed and exported rows.

    Parameters
    ----------
    table : pandas.DataFrame
        Sorted pair result table assembled by render_pairs().
    filter_key : str
        Report identifier used to keep live and demo selections separate.

    Returns
    -------
    pandas.DataFrame
        For example, a minimum score of 7 keeps DataFrame({"Pair score": [8]}).
    """
    keep = pd.Series(True, index=table.index)
    # Use equal-width groups and align each minimum with its maximum.
    row_width = 4
    for start in range(0, len(NUMERIC_RESULT_COLUMNS), row_width):
        columns = st.columns(row_width, gap="small")
        for column, name in zip(columns, NUMERIC_RESULT_COLUMNS[start:start + row_width]):
            column.caption(name)
            low, high = column.columns(2, gap="small")
            minimum = low.number_input(
                f"{name} minimum", value=None, key=f"{filter_key}:min:{name}",
                label_visibility="collapsed", placeholder="Min",
                help=f"Minimum {name.lower()}, inclusive.",
            )
            maximum = high.number_input(
                f"{name} maximum", value=None, key=f"{filter_key}:max:{name}",
                label_visibility="collapsed", placeholder="Max",
                help=f"Maximum {name.lower()}, inclusive.",
            )
            numeric = pd.to_numeric(table[name], errors="coerce")
            if minimum is not None:
                keep &= numeric.ge(minimum)
            if maximum is not None:
                keep &= numeric.le(maximum)
    return table.loc[keep]


def ranking_columns(ranking):
    """Format score fields for the table and CSV.

    Parameters
    ----------
    ranking : dict or None
        Selected pathway assessment from the ranked degrader report.

    Returns
    -------
    dict
        Example: {"Pair score": 7.25, "Effect strength": 8, "Safety": 7,
        "Specificity": 6, "Compound suitability": 8}.
    """
    score = ranking["score"] if ranking else None
    components = ranking["components"] if ranking else {}
    return {
        "Pair score": round(score, 2) if score is not None else None,
        **{label: round(components[key], 2) if components.get(key) is not None else None
           for label, key in (("Effect strength", "effect"), ("Safety", "safety"),
                              ("Specificity", "specificity"),
                              ("Compound suitability", "compound"))},
    }


def score_status(ranking):
    """Label the selected assessment from rank_pairs() or a missing assessment.

    Parameters
    ----------
    ranking : dict or None
        Chosen assessment from the summarized result.

    Returns
    -------
    str
        Example: "Provisional".
    """
    if not ranking or ranking["score"] is None:
        return "Unavailable"
    return "Provisional" if ranking["provisional"] else "Complete"


def pathway_rank(pair, pathway):
    """Return the best pre-safety rank for a pair in one pathway, e.g. 3."""
    return min(
        (item["rank"] for item in pair["assessments"]
         if item["pathway"] == pathway and item.get("rank") is not None),
        default=None,
    )


def render_review(jobs, report, screen_id, busy):
    """Review selected live pairs. Example result: 'Incomplete search · 1 publication'."""
    st.subheader("Conjugation review")
    if not screen_id:
        st.info("Run a live screen to choose pairs for conjugation review.")
        return
    covered = {pair["pair_id"]: pair for pair in report["pairs"] if pair["coverage"] == "both"}
    if not covered:
        st.info("This screen has no pairs with a degrader match for both targets.")
        return
    selected = st.multiselect(
        "Fully covered pairs", covered, format_func=lambda key: pair_label(covered[key]),
        max_selections=10, key=f"review:{screen_id}",
        help="Each target must have at least one degrader match.",
    )
    if st.button("Run conjugation review", type="primary", disabled=busy or not selected):
        submit(jobs, "review", {"screen_id": screen_id, "pair_ids": selected})
    for pair in st.session_state.get("review_report", ()):
        st.markdown(f'**{pair["pair_id"]}**')
        label = "Incomplete search" if pair["search_status"] == "partial" else "Search complete"
        st.caption(f'{label} · {len(pair["publications"])} publications · {len(pair["reactions"])} reaction leads')
        for article in pair["publications"]:
            for passage in article["passages"]:
                st.write(passage["text"])
                if urlsplit(passage["source_url"]).scheme in {"http", "https"}:
                    st.link_button(article["title"] or "Original source", passage["source_url"])
        for reaction in pair["reactions"]:
            if urlsplit(reaction["source_url"]).scheme in {"http", "https"}:
                st.link_button(f'Reaction record {reaction["reaction_id"]}', reaction["source_url"])


def main():
    """Render the pilot app. Example start: 'DualTarget screening' with the MEL report."""
    st.set_page_config(page_title="DualTarget screening", layout="wide")
    st.title("DualTarget screening")
    st.caption("Research workspace for target pair screening and conjugation review")
    with st.expander(
        "Which pathway should I choose?",
        expanded=not st.session_state.get("screen_started", False),
    ):
        st.html(APP_DIR / "static" / "pathway-guide.html")
    busy = "pending" in st.session_state
    local_mode = os.getenv("DUALTARGET_LOCAL_WORKSPACE") == "1"
    if local_mode:
        data_dir = render_local_setup(busy)
        jobs, local, _ = workspace(data_dir, None, "", None)
    else:
        try:
            config = st.secrets.get("data_bundle", {})
        except StreamlitSecretNotFoundError:
            config = {}
        data_dir = Path(os.getenv("DUALTARGET_DATA_DIR", str(ROOT / "data"))).resolve()
        if config and not config.get("url"):
            st.warning("Add data_bundle.url to Streamlit Secrets to enable live screening.")
        try:
            jobs, local, _ = workspace(
                data_dir, config.get("url"), config.get("sha256", ""), config.get("token"),
            )
        except Exception as error:
            # Older loaders have no typed, credential-safe diagnostic.
            safe_error = getattr(cloud_data, "DataBundleError", ())
            detail = f" {error}" if isinstance(error, safe_error) else ""
            if isinstance(error, HTTPError) and error.response is not None:
                status = error.response.status_code
                detail = f" The storage server returned HTTP {status}."
                if status in (401, 403, 404):
                    detail += (
                        " Check that data_bundle.url points to the ZIP download "
                        "and data_bundle.token can read that repository."
                    )
            logging.warning("Cloud data provisioning failed (%s).%s",
                            type(error).__name__, detail)
            st.warning(f"Could not load the host data bundle.{detail} "
                       "The saved demo is available.")
            jobs, local, _ = workspace(data_dir, None, "", None)
    render_screen(jobs, local, busy, local_mode)
    pending_kind = st.session_state.get("pending_kind")
    error_kind, error = st.session_state.get("job_error", (None, None))
    screen_id = st.session_state.get("active_screen_id")
    report = st.session_state.get("live_report")
    pairs_tab, review_tab = st.tabs(
        ["Pair report", "Conjugation review"], key="report_tab", on_change="rerun",
    )
    with pairs_tab:
        if pending_kind == "screen":
            search_progress(jobs)
        elif error_kind == "screen":
            st.error(error)
        if report:
            render_pairs(report, demo=False)
        if st.session_state.get("screen_started"):
            demo_panel = st.expander(
                "Saved MEL demo", key="saved_demo", on_change="rerun",
            )
            if demo_panel.open:
                with demo_panel:
                    render_pairs(demo_report(), demo=True)
        else:
            render_pairs(demo_report(), demo=True)
    with review_tab:
        if pending_kind == "review":
            search_progress(jobs)
        elif error_kind == "review":
            st.error(error)
        elif "review_report" in st.session_state:
            reviewed = st.session_state.review_report
            publication_count = sum(len(pair["publications"]) for pair in reviewed)
            reaction_count = sum(len(pair["reactions"]) for pair in reviewed)
            partial = sum(pair["search_status"] == "partial" for pair in reviewed)
            summary = (
                f"{len(reviewed)} pairs reviewed · {publication_count} publication matches "
                f"· {reaction_count} reaction leads"
            )
            if partial:
                st.warning(f"Review finished with incomplete evidence for {partial} "
                           f"of {len(reviewed)} pairs. {summary}.")
            else:
                st.success(f"Conjugation review finished. {summary}.")
        render_review(jobs, report, screen_id, busy)


if __name__ == "__main__":
    main()
