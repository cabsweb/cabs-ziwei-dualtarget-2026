"""Streamlit Community Cloud entry point for the screening pilot."""

from pathlib import Path
import json
import logging
import os
import sys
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


APP_DIR = Path(__file__).resolve().parent
DISCOVERY, SPECIFICITY, SAFETY, CATALOGS = DATA_GROUPS.values()
EXPRESSION = (
    "cancer_specificity.parquet", "cancer_cohort_mapping.json",
    "xena_preprocessing_audit.json",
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
        st.session_state.pop("job_error", None)
        st.rerun()


@st.fragment(run_every="2s")
def search_progress(jobs):
    """Poll the active session job. Example: 'Screening target safety'."""
    job_id = st.session_state.pending
    job = jobs.get(job_id)
    if job and job["status"] == "running":
        st.info(job["stage"], icon="⏳")
        return
    del st.session_state.pending
    if not job or job["status"] == "error":
        st.session_state.job_error = job["stage"] if job else "This search is no longer available."
    elif job["kind"] == "screen":
        report = job["result"]
        st.session_state.active_screen_id = job_id
        st.session_state.live_report = {
            "cancer": report["cancer"]["name"],
            "pairs": [summarize_pair(pair, report["compounds"]) for pair in report["pairs"]],
            "warnings": report["warnings"],
            "excluded_count": report["excluded_count"],
        }
        st.session_state.pop("review_report", None)
    else:
        st.session_state.review_report = job["result"]["pairs"]
    st.rerun()


def render_screen(jobs, data_dir, busy):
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

    search, coverage = st.columns([2, 1])
    term = search.text_input("Find a gene or UniProt ID").strip().casefold()
    selected_coverage = coverage.selectbox(
        "Coverage", ["all", *COVERAGE], format_func=lambda value: COVERAGE.get(value, "All"),
    )
    matches = {
        pair["pair_id"]: pair for pair in pairs
        if (selected_coverage == "all" or pair["coverage"] == selected_coverage)
        and term in pair_label(pair).casefold()
    }
    if not matches:
        st.info("No pairs match the current screen and filters.")
        return
    table = pd.DataFrame([
        {
            "Target A": pair["targets"][0]["gene"], "Target B": pair["targets"][1]["gene"],
            "Pair ID": pair["pair_id"], "Pathway": pair["pathway"],
            "Coverage": COVERAGE.get(pair["coverage"], "Unknown"),
            **({} if demo else {"Safety": score_label(pair)}),
        }
        for pair in matches.values()
    ])
    st.dataframe(table, hide_index=True)
    st.download_button("Export filtered pairs", table.to_csv(index=False), "dual-target-pairs.csv", "text/csv")
    if not demo:
        key = st.selectbox("Inspect a pair", matches, format_func=lambda key: pair_label(matches[key]))
        pair = matches[key]
        with st.expander("Degrader and safety details"):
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
                fields.append("Score unavailable" if assessment["score"] is None else f'{assessment["score"]} / 10')
                fields.append(assessment.get("status"))
                st.write(" · ".join(filter(None, fields)))


def render_review(jobs, report, screen_id, busy):
    """Review selected live pairs. Example result: 'Incomplete search · 1 publication'."""
    st.subheader("Conjugation review")
    if not screen_id:
        st.info("Run a live screen to choose pairs for conjugation review.")
        return
    covered = {pair["pair_id"]: pair for pair in report["pairs"] if pair["coverage"] == "both"}
    selected = st.multiselect(
        "Fully covered pairs", covered, format_func=lambda key: pair_label(covered[key]),
        max_selections=10, key=f"review:{screen_id}",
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
    busy = "pending" in st.session_state
    render_screen(jobs, local, busy)
    if busy:
        search_progress(jobs)
    if st.session_state.get("job_error"):
        st.error(st.session_state.job_error)
    screen_id = st.session_state.get("active_screen_id")
    mode = st.radio(
        "Report", ["Live results", "Saved MEL demo"] if screen_id else ["Saved MEL demo"],
        horizontal=True, label_visibility="collapsed",
    )
    demo = mode == "Saved MEL demo"
    report = demo_report() if demo else st.session_state.live_report
    pairs_tab, review_tab = st.tabs(["Pair report", "Conjugation review"])
    with pairs_tab:
        render_pairs(report, demo)
    with review_tab:
        render_review(jobs, report, None if demo else screen_id, busy)


if __name__ == "__main__":
    main()
