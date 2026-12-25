"""Streamlit workspace entry point for local and hosted screening."""

from pathlib import Path
import json
import logging
import os
import sys
from time import monotonic
from urllib.parse import urlsplit

import pandas as pd
import streamlit as st
from streamlit.errors import StreamlitSecretNotFoundError

# Streamlit executes this file directly, including from GitHub checkouts.
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.web.app import DATA_GROUPS, summarize_pair
from tools.web.cloud_data import provision_data
from tools.web.jobs import Jobs, ONTOLOGY
from tools.web.launch_local import load_data_dir, save_data_dir
from tools.ranking.scoring import COMPONENTS, assessment_sort_key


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


@st.cache_resource(show_spinner=False)
def workspace(data_dir, url, checksum, _token):
    """Keep one host-side data directory and worker registry across sessions.

    Returns
    -------
    tuple
        Example: (Jobs(...), Path("data"), None) for an operator-owned directory.
    """
    bundle = provision_data(url, checksum, ALLOWED, _token) if url else None
    local = Path(bundle.name) / "data" if bundle else data_dir
    return Jobs(local, local / "saved_report.json"), local, bundle


@st.cache_data(show_spinner=False)
def demo_report():
    """Read the compact MEL demo. Example: {"eligible_count": 11604, "pairs": [...]}."""
    return json.loads((APP_DIR / "mel_demo.json").read_text(encoding="utf-8"))


def score_label(pair):
    """Summarize pathway assessments. Example: '3.33 / 10 · Insufficient evidence'."""
    assessments = pair.get("assessments", [])
    if len(assessments) > 1:
        return "See details"
    if not assessments or assessments[0]["score"] is None:
        return "—"
    assessment = assessments[0]
    label = f'{assessment["score"]} / 10'
    if assessment.get("status") == "insufficient":
        label += " · Insufficient evidence"
    return label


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
            "pairs": [summarize_pair(pair, report["compounds"]) for pair in report["pairs"]],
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
                    for key in ("active_screen_id", "live_report", "review_report", "job_error"):
                        st.session_state.pop(key, None)
                st.rerun()
        st.caption("The folder is remembered for this checkout.")
    return data_dir


def render_screen(jobs, data_dir, busy, local_mode):
    """Render the screening form and host readiness. Example: 'Run screen'."""
    st.sidebar.header("New screen")
    pathway = st.sidebar.selectbox(
        "Pathway", ["both", "SL", "RIPTAC-like"],
        format_func=lambda value: {"both": "Both pathways", "SL": "Synthetic lethality"}.get(value, value),
    )
    missing = sorted(name for name in REQUIRED[pathway] if not (data_dir / name).is_file())
    with st.sidebar.form("screen"):
        cancer = st.text_input("Cancer name or OncoTree code", placeholder="MEL", max_chars=100)
        limit = st.number_input("Candidates per pathway", min_value=1, max_value=50, value=20)
        run = st.form_submit_button("Run screen", type="primary", disabled=busy or bool(missing))
    if missing:
        if local_mode:
            st.sidebar.info("Add the missing files to your data folder to enable live screening.")
        else:
            st.sidebar.info("Live screening is unavailable until the operator provisions the data.")
        with st.sidebar.expander(f"{len(missing)} missing files"):
            for name in missing:
                st.code(name, language=None)
    if run:
        if not cancer.strip():
            st.sidebar.error("Enter a cancer name or OncoTree code.")
        else:
            submit(jobs, "screen", {"cancer": cancer.strip(), "pathway": pathway, "limit": limit})


def render_pairs(report, demo):
    """Show metrics and filter pairs. Example: '228 Both targets covered'."""
    pairs = report["pairs"]
    st.subheader(report["cancer"])
    if demo:
        st.caption(f"Saved MEL screen · {len(pairs)} example pairs shown below")
    columns = st.columns(3)
    columns[0].metric("Eligible pairs", f'{report.get("eligible_count", len(pairs)):,}')
    covered = report.get("fully_covered_count", sum(pair["coverage"] == "both" for pair in pairs))
    columns[1].metric("Both targets covered", f"{covered:,}")
    shared = report.get("shared_count", sum(pair["shared_compounds"] > 0 for pair in pairs))
    columns[2].metric("Pairs with a shared degrader hit", f"{shared:,}")
    if report.get("excluded_count"):
        st.caption(f'{report["excluded_count"]} candidate records excluded by safety.')
    for warning in report.get("warnings", ()):
        st.warning(warning)

    for pathway, counts in report.get("pathway_stats", {}).items():
        unit = "orientations" if pathway == "RIPTAC-like" else "pairs"
        st.write(
            f'**{pathway} completed** · {counts["candidates"]:,} {unit} found · '
            f'{counts["shortlisted"]:,} screened for safety · {counts["eligible"]:,} passed'
        )
        if pathway == "RIPTAC-like":
            st.caption(f'{counts["anchors"]:,} qualifying anchors · {counts["effectors"]:,} qualifying effectors')
            if not counts["candidates"]:
                st.info("RIPTAC-like search completed with no anchor–effector orientations.")
    if not demo:
        with st.expander("How pairs are ranked"):
            st.write(" · ".join(f"{label} {weight}%" for label, weight in COMPONENTS.values()))
            st.caption(
                "The table uses the best assessment for the selected pathway. "
                "Complete scores come first. Provisional scores use the available components. "
                "The SL and RIPTAC-like shortlist ranks show the order before safety screening."
            )

    filter_key = "demo" if demo else st.session_state.get("active_screen_id", "live")
    search, pathway_filter = st.columns([2, 1])
    term = search.text_input(
        "Find a gene or UniProt ID", key=f"{filter_key}:gene_search"
    ).strip().casefold()
    selected_pathway = pathway_filter.selectbox(
        "Pathway", ["All", "SL", "RIPTAC-like", "Both pathways"],
        key=f"{filter_key}:pathway",
    )
    assessment_pathway = "All" if selected_pathway == "Both pathways" else selected_pathway
    matching_pairs = [
        pair for pair in pairs
        if term in pair_label(pair).casefold()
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
    if not matches:
        st.info("No pairs match the current screen and filters.")
        return
    table = pd.DataFrame([
        {
            "Target A": pair["targets"][0]["gene"], "Target B": pair["targets"][1]["gene"],
            "Pair ID": pair["pair_id"], "Pathway": pair["pathway"],
            "Coverage": COVERAGE.get(pair["coverage"], "Unknown"),
            **({} if demo else {
                **ranking_columns(rankings[pair["pair_id"]]),
                "SL shortlist rank": pathway_rank(pair, "SL"),
                "RIPTAC-like shortlist rank": pathway_rank(pair, "RIPTAC-like"),
                "Safety": score_label(pair),
            }),
        }
        for pair in matches.values()
    ])
    table = filter_columns(table, filter_key)
    if table.empty:
        st.info("No pairs match the current column filters.")
        return
    st.dataframe(table, hide_index=True)
    st.download_button(
        "Export filtered pairs", table.to_csv(index=False),
        "dual-target-pairs.csv", "text/csv", key=f"{filter_key}:export",
    )
    if not demo:
        key = st.selectbox(
            "Inspect a pair", table["Pair ID"].tolist(),
            format_func=lambda key: pair_label(matches[key]),
        )
        pair = matches[key]
        with st.expander("Score, degrader and safety details"):
            for target in pair["targets"]:
                st.markdown(f'**{target["gene"]}** · {target["compound_count"]} catalog matches')
                for name in target["compound_names"]:
                    st.write(name)
            for assessment in pair["assessments"]:
                orientation = (
                    f'{assessment["anchor"]} → {assessment["effector"]}'
                    if assessment.get("anchor") else ""
                )
                fields = [assessment["pathway"], orientation]
                if assessment.get("rank"):
                    fields.append(f'Shortlist rank {assessment["rank"]}')
                safety = assessment["score"]
                fields.append("Safety unavailable" if safety is None else f"Safety {safety} / 10")
                fields.append(assessment.get("status"))
                st.write(" · ".join(filter(None, fields)))
                ranking = assessment.get("ranking")
                if ranking:
                    summary = ranking_columns(ranking)
                    score = summary["Pair score"]
                    label = "Score unavailable" if score is None else f"{score:.2f} / 10"
                    st.caption(f'{label} · {summary["Score status"]} · '
                               f'{summary["Weight assessed (%)"]}% weight assessed')
                    for component, value in ranking["components"].items():
                        label, weight = COMPONENTS[component]
                        points = "Unavailable" if value is None else f"{value:.2f} / 10"
                        note = (" · Incomplete evidence"
                                if component in ranking["incomplete_components"] else "")
                        st.write(f"{label} ({weight}%) · {points}{note}")


def filter_columns(table, filter_key):
    """Apply independent column filters to the displayed and exported rows.

    Parameters
    ----------
    table : pandas.DataFrame
        Sorted pair result table assembled by render_pairs().
    filter_key : str
        Report identifier used to keep live and demo selections separate.

    Returns
    -------
    pandas.DataFrame
        Example selecting Both targets: DataFrame({"Coverage": ["Both targets"]}).
    """
    keep = pd.Series(True, index=table.index)
    with st.expander("Filter result columns"):
        columns = st.columns(3)
        names = table.columns.drop("Pathway")
        # Offer every value from the current pathway and gene search.
        for index, name in enumerate(names):
            values = table[name]
            options = sorted(values.dropna().unique().tolist())
            if values.isna().any():
                options.append("Unavailable")
            selected = columns[index % len(columns)].multiselect(
                name, options, key=f"{filter_key}:filter:{name}",
                placeholder="All values",
            )
            if selected:
                keep &= values.isin(selected) | (
                    values.isna() & ("Unavailable" in selected)
                )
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
        Example: {"Pair score": 7.25, "Score status": "Provisional",
        "Weight assessed (%)": 80}.
    """
    score = ranking["score"] if ranking else None
    status = "Unavailable"
    if score is not None:
        status = "Provisional" if ranking["provisional"] else "Complete"
    return {
        "Pair score": round(score, 2) if score is not None else None,
        "Score status": status,
        "Weight assessed (%)": ranking["assessed_weight"] if ranking else None,
    }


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
        try:
            jobs, local, _ = workspace(
                data_dir, config.get("url"), config.get("sha256", ""), config.get("token"),
            )
        except Exception as error:
            # Keep the saved demo usable and avoid writing signed URLs to app logs.
            logging.warning("Cloud data provisioning failed (%s)", type(error).__name__)
            st.warning("Could not load the host data bundle. The saved demo is available.")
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
            st.success("Conjugation review finished.")
        render_review(jobs, report, screen_id, busy)


if __name__ == "__main__":
    main()
